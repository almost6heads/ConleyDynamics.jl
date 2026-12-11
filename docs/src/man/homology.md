# Homology

Conley's theory for the qualitative study of dynamical systems is based
on fundamental concepts from algebraic topology. One of these is homology,
which studies the topological properties of spaces using algebraic means.
As part of [ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl)
a number of homology methods are included. The first of these is based on
the persistence algorithm described in [edelsbrunner:harer:10a](@cite), 
which is based on matrix reductions. In addition, we have
implemented a version of the method described in [harker:etal:14a](@cite),
which is based on Morse reductions. Finally, a parallelized version of
the Morse reduction algorithm is provided. All of these methods have
been extended to work for arbitrary Lefschetz complexes over either the
rationals or a finite field of prime order. For more serious applications,
one could use professional implementations such as *Gudhi*,
see [gudhi:24a](@cite).

Most of the functions in this chapter return Betti numbers, i.e., they
count the holes of a complex. In some applications one also needs to
know where these holes are, and this information is contained in
explicit cycles which represent a basis of the homology. Such cycles
can be computed with the functions [`homology_generators`](@ref) and
[`relative_homology_generators`](@ref), which are discussed in the
section on [Homology Generators](@ref).

## Lefschetz Complex Homology

The most important notion of homology used in
[ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl)
is *Lefschetz homology*. It generalizes both *simplicial homology* as 
described in [munkres:84a](@cite), and *cubical homology* in the sense
of [kaczynski:etal:04a](@cite). In order to fix our notation, we provide
a brief introduction in the following. For more details, see
[lefschetz:42a](@cite).

As we saw earlier, a Lefschetz complex ``X`` is a collection of cells
with associated nonnegative dimensions, together with a boundary map
``\partial`` which is induced by the incidence coefficient map ``\kappa.``
The fundamental idea behind homology is to turn this underlying information
into an algebraic form in such a way that the boundary map becomes a linear
map. For this, define the *``k``-th chain group* as

```math
   C_k(X) = \left\{ \sum_{i=1}^m \alpha_i \sigma_i \; : \;
   \alpha_1, \ldots, \alpha_m \in F \;\;\text{ and }\;\;
   \sigma_1, \ldots, \sigma_m \in X_k \right\} .
```

Since ``X_k`` denotes the collection of all cells of dimension
``k,`` this definition can be rephrased by saying that ``C_k(X)`` consists
of all formal linear combinations of ``k``-dimensional cells with coefficients
in the underlying field ``F.`` It is not difficult to see that ``C_k(X)`` is
in fact a vector space over ``F.`` Moreover, its dimension is equal to the
number of ``k``-dimensional cells in ``X.`` The collection of all chain
groups is ``C(X) = (C_k(X))_{k \in {\mathbb Z}},`` where we let
``C_k(X) = \{ 0 \}`` for all ``k < 0`` and ``k > \dim X.``

We now turn our attention to the boundary map. It was already explained how
the incidence coefficient map ``\kappa`` can be used to define the boundary
``\partial \sigma \in C_{k-1}(X)`` for every ``k``-dimensional cell
``\sigma \in X_k.`` If one further defines

```math
   \partial \left( \sum_{i=1}^m \alpha_i \sigma_i \right) =
   \sum_{i=1}^m \alpha_i \partial\sigma_i \in C_{k-1}(X)
   \quad\text{ for }\quad
   \sum_{i=1}^m \alpha_i \sigma_i \in C_k(X) \; ,
```

then one obtains a map ``\partial : C_k(X) \to C_{k-1}(X).`` It is not 
difficult to verify that this map is both well-defined and linear.
Sometimes, we write ``\partial_k`` instead of ``\partial`` to emphasize
that we consider the boundary map defined on the ``k``-th chain group
``C_k(X).``

Altogether, the above definitions have equipped us with a sequence
of vector spaces and maps between them in the form

```math
   \ldots \stackrel{\partial_{k+2}}{\longrightarrow}
   C_{k+1}(X) \stackrel{\partial_{k+1}}{\longrightarrow}
   C_{k}(X) \stackrel{\partial_{k}}{\longrightarrow}
   C_{k-1}(X) \stackrel{\partial_{k-1}}{\longrightarrow} \ldots
   \stackrel{\partial_{1}}{\longrightarrow}
   C_0(X) \stackrel{\partial_{0}}{\longrightarrow} \{ 0 \}
   \stackrel{\partial_{-1}}{\longrightarrow} \ldots ,
```

and the properties of a Lefschetz complex further imply that

```math
   \partial_k \circ \partial_{k+1} = 0
   \quad\text{ for all }\quad
   k \in {\mathbb Z} .
```

In other words, the pair ``(C(X), \partial)`` is a *chain complex*,
which consists of a sequence of vector spaces over ``F`` and linear
maps between them. Recall from linear algebra that any linear map
induces two important subspaces, which in the context of algebraic
topology are given special names as follows.

- The elements of the subspace ``Z_k(X) = \mathrm{ker}\;
  \partial_k`` are called the *``k``-cycles* of ``X.``
- The elements of the subspace ``B_k(X) = \mathrm{im}\;
  \partial_{k+1}`` are called the *``k``-boundaries* of ``X.``

Both of these vector spaces are subspaces of the ``k``-th chain
group ``C_k(X).`` Furthermore, in view of the above identity
``\partial_k \circ \partial_{k+1} = 0,`` one immediately obtains
the subspace inclusion ``B_k(X) \subset Z_k(X).`` We can
therefore define the quotient space

```math
   H_k(X) \; = \;
   Z_k(X) / B_k(X) \; = \;
   \mathrm{ker}\;\partial_k / \mathrm{im}\;\partial_{k+1} .
```

This vector space is called the *``k``-th homology group* of the
Lefschetz complex ``X.`` It is again a vector space over ``F,``
and therefore its dimension provides important information. In
view of this, the dimension of the ``k``-th homology group ``H_k(X)``
is called the *``k``-th Betti number of ``X``*, and abbreviated
as ``\beta_k(X) = \dim H_k(X).``

In order to shed some light on the actual meaning of homology,
and in particular the Betti numbers, we turn to an example.
Consider the simplicial complex `sc` that was already introduced
in the [Tutorial](@ref), and which can be created using the commands

```julia
labels = ["A","B","C","D","E","F"]
simplices = [["A","B"],["A","C"],["B","C"],["B","D"],["D","E","F"]]
sc = create_simplicial_complex(labels,simplices)
```

This two-dimensional simplicial complex is shown in the figure from the
tutorial, with a hollow triangle `ABC` and a filled triangle `DEF`.

![The simplicial complex from the tutorial](img/tutorialsimplex.png)

For simplicity, we consider the associated Lefschetz complex ``X``
over the field ``F = GF(2).`` Then chains in a chain group are just
a sum of individual cells of the same dimension.

In this simple example, one can determine the cycles and boundaries
for ``k=1`` directly. The vector space ``Z_1(X)`` of ``1``-cycles
contains the two nonzero chains
``c_1 = \mathrm{AB} + \mathrm{BC} + \mathrm{AC}`` and
``c_2 = \mathrm{DE} + \mathrm{EF} + \mathrm{DF},``
since one can verify that ``\partial c_1 = \partial c_2 = 0.``
These are, however, not all nontrivial ``1``-cycles, as their sum
``c_1 + c_2`` is another one. Thus, the first cycle group is given by
``Z_1(X) = \{ 0, c_1, c_2, c_1 + c_2 \}.`` It is a vector space over
``F = GF(2)`` of dimension two, and any two nonzero elements of
``Z_1(X)`` form a basis. What about the ``1``-boundaries? The
simplicial complex ``X`` contains only one ``2``-cell, namely
``\mathrm{DEF},`` and its boundary is given by the chain ``c_2.``
Thus, the first boundary group is given by ``B_1(X) = \{ 0, c_2 \},``
which is a one-dimensional vector space over ``F.``

Combined, one can show that the first homology group ``H_1(X)``
consists of the two equivalence classes

```math
   H_1(X) = \left\{ B_1(X) , \; c_1 + B_1(X) \right\} \; ,
```

where the class ``B_1(X)`` is the zero element in ``H_1(X).``
This implies that the first homology group is one-dimensional,
and we have ``\beta_1(X) = 1.`` In some sense, the basis element
of ``H_1(X),`` which is the unique nonzero equivalence class
given by ``c_1 + B_1(X),`` is *represented* by the cycle ``c_1.``

The above mathematically precise description can be summarized as
follows. All three nontrivial cycles in ``Z_1(X)`` have the potential
to enclose two-dimensional holes in the simplicial complex ``X,``
since they are chains without boundary. However, some of these
potential holes have been filled in by two-dimensional cells. Thus,
while ``c_1`` does indeed represent a hole, the chain ``c_2``
does not, since its interior is filled in by ``\mathrm{DEF}.``
Note that the cycle ``c_1 + c_2`` does not create a second hole,
since we have ``(c_1 + c_2) - c_1 = c_2 \in B_1(X).`` In other
words, the first Betti number counts the number of independent
holes in the complex ``X.``

One can extend this discussion also to other dimensions and to
general Lefschetz complexes ``X.`` In this way, one obtains the
following informal interpretations of the Betti numbers.

- ``\beta_0(X)`` counts the number of *connected components*
  of ``X,``
- ``\beta_1(X)`` counts the number of independent *holes* 
  in ``X,``
- ``\beta_2(X)`` counts the number of independent *cavities*
  in ``X.``

In general, one can show that ``\beta_k(X)`` represents the
number of independent ``k``-dimensional holes in the
Lefschetz complex ``X.`` For more details, see [munkres:84a](@cite).

The package
[ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl)
provides two methods to compute standard homology, both of which use
the function name `homology`.

- In the first version, [`homology`](@ref) expects one input argument `lc`,
  which has to be of the Lefschetz complex type [`LefschetzComplex`](@ref).
  It returns a vector `betti` of integers, whose length is one more than 
  the dimension of the complex. The ``k``-th Betti number ``\beta_k(X)``
  is returned in `betti[k+1]`.
- In the second version, [`homology`](@ref) expects two input arguments,
  namely an underlying Lefschetz complex `lc` as above, together with an 
  argument of type [`Cells`](@ref), which describes a locally closed
  subset of `lc`. In this case, the function returns the homology of
  the associated subcomplex.

In both versions of this function, one can also specify the optional
argument `algorithm`, which has to be of type `String`. It selects the
method used for computing homology.

* `algorithm = "matrix"` selects the standard matrix algorithm,
  as for example described in [edelsbrunner:harer:10a](@cite),
* `algorithm = "morse"` selects an algorithm based on Morse
  reductions, inspired by [harker:etal:14a](@cite), and
* `algorithm = "pmorse"` selects a parallelized algorithm based
  on Morse reductions.

By default, the function uses the Morse reduction algorithm `morse`.

We would like to point out that the field ``F`` is implicit in the
data structure for the Lefschetz complex ``X,`` and therefore it does
not have to be specified. It can always be queried using the function
[`lefschetz_field`](@ref). For the above example one obtains

```julia
julia> homology(sc)
3-element Vector{Int64}:
 1
 1
 0
```

This clearly gives the correct Betti numbers, as we have already seen
that this simplicial complex has one hole, and it is obviously connected.

![Sample simplicial complex](img/lefschetzex2.png)

The simplicial complex with vertices `A` to `H`, which consists of a hollow
triangle, two filled triangles, and a square without interior, as shown in
the figure of the sample simplicial complex, can be created using the
commands

```julia
labels2 = ["A","B","C","D","E","F","G","H"]
simplices2 = [["A","B"],["A","F"],["B","F"],["B","C","G"],["D","E","H"],["C","D"],["G","H"]]
sc2 = create_simplicial_complex(labels2,simplices2)
```

and its homology can then be determined as follows.

```julia
julia> homology(sc2)
3-element Vector{Int64}:
 1
 2
 0
```

This complex is also connected, and therefore one has ``\beta_0(X) = 1.``
However, this time one obtains two independent holes, which results in
``\beta_1(X) = 2.``

![Sample cubical complex](img/lefschetzex4.png)

Similarly, the cubical complex depicted in the figure of the sample cubical
complex, with two filled squares, can be generated via

```julia
cubes = ["00.11", "01.01", "02.10", "11.10", "11.01", "22.00", "20.11", "31.01"]
cc = create_cubical_complex(cubes)
```

and its Betti numbers are given by

```julia
julia> homology(cc)
3-element Vector{Int64}:
 2
 1
 0
```

In  this case, the complex has two components and one hole. As a final example,
consider a simplicial complex which consists of the manifold boundary of a 
single cube. Such a complex can be generated using the commands

```julia
cc2,~ = create_cubical_box(1, 1, 1)
mbcells = manifold_boundary(cc2)
cc2bnd = lefschetz_subcomplex(cc2, mbcells)
```

This time, the homology of the resulting cubical complex is given
by the Betti numbers

```julia
julia> homology(cc2bnd)
3-element Vector{Int64}:
 1
 0
 1
```

This complex is connected and has no holes, but it does have one
cavity. As shown, these observations translate into the Betti numbers
``\beta_0(X) = 1`` and ``\beta_1(X) = 0,`` as well as ``\beta_2(X) = 1.``

Beyond these simple illustrative examples, homology can be a useful
tool in a variety of applied settings. For example, it can be used to
quantify the evolution of material microstructures during phase
separation processes, see for example [gameiro:etal:05a](@cite).

## Relative Homology

For the definition of the Conley index of an isolated invariant set
another notion of homology is essential, namely *relative homology*.
For this, we assume that ``X`` is a Lefschetz complex, and
``Y \subset X`` is a closed subset. In other words, for every 
cell in ``Y,`` all of its faces are contained in ``Y`` as well. 
Then *relative homology* defines a sequence of groups
``H_k(X,Y)`` for ``k \in \mathbb{Z}`` which basically measures
the topological properties of ``X`` if the subset ``Y`` is contracted
to a point and then forgotten.

This admittedly very vague definition can be made precise in a number
of ways. Two of these can easily be described.

- We have already seen that any locally closed subset of a Lefschetz
  complex is again a Lefschetz complex. Since the subset ``Y \subset X``
  is closed, its complement ``X \setminus Y`` is open, and hence locally
  closed as well. Thus, the complement ``X \setminus Y`` is again a Lefschetz
  complex. It has been shown in [mrozek:batko:09a; Theorem 3.5](@cite)
  that then
  ```math
     H_k(X,Y) \cong H_k(X \setminus Y)
     \quad\text{ for all }\quad
     k \in \mathbb{Z} .
  ```
  In other words, the *relative homology* of the pair ``(X,Y)`` is just
  the regular homology of the Lefschetz complex given by the set
  ``X \setminus Y,`` with the incidence coefficient map inherited 
  from ``X.``
- On a more topological level, one can also think of the relative
  homology of ``(X,Y)`` in the following way. In the complex ``X,``
  identify all cells in ``Y`` to a single point, in the sense of
  the *quotient space* ``X / Y`` defined in a standard topology course.
  Then one can show that
  ```math
     H_k(X,Y) \cong \tilde{H}_k(X / Y)
     \quad\text{ for all }\quad
     k \in \mathbb{Z} ,
  ```
  where ``\tilde{H}_k(Z)`` denotes the *reduced homology* of a space
  ``Z.`` While the details of this latter notion of homology can be
  found in [munkres:84a; Section 7](@cite), for our purposes it suffices
  to note that the Betti numbers in reduced homology can be obtained
  from the ones in regular homology by decreasing the ``0``-th Betti
  number by ``1,`` and keeping all other Betti numbers unchanged.

The precise mathematical definition of relative homology can be found
in [munkres:84a; Section 9](@cite), and it is briefly introduced in the
following. Since the ``k``-th chain group of a Lefschetz complex consists
of all formal linear combinations of ``k``-dimensional cells, one can
consider the vector space ``C_k(Y)`` as a subspace of ``C_k(X).`` Thus,
it makes sense to form the quotient groups

```math
   C_k(X,Y) = C_k(X) / C_k(Y)
```

as in linear algebra. Moreover, if one considers a class ``[x] \in
C_k(X,Y)`` represented by some ``x \in C_k(X),`` then the definition

```math
   \partial [x] = [\partial x] \in C_{k-1}(X, Y)
   \quad\text{ for }\quad
   [x] \in C_k(X, Y)
```

gives a well-defined linear map ``\partial : C_k(X,Y) \to C_{k-1}(X,Y)``
which satisfies ``\partial \circ \partial = 0.`` In other words, the
collection ``(C_k(X,Y))_{k \in \mathbb{Z}}`` equipped with this boundary
operator ``\partial`` is a chain complex, and its associated homology
groups ``H_k(X,Y)`` are called the *relative homology groups of the
pair ``(X,Y)``*. Notice that by forming the quotient spaces
``C_k(X) / C_k(Y),`` the chains in the subspace are all identified
and set to zero, as mentioned earlier.

In [ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl),
relative homology can be computed using [`relative_homology`](@ref).
There are two possible ways to invoke this function.

- The method
  [`relative_homology(lc::LefschetzComplex, subc::Cells)`](@ref)
  expects a Lefschetz complex `lc` which represents ``X,`` together
  with a list of cells `subc`. The closure of this cell list
  determines the closed subcomplex ``Y.``
- The method
  [`relative_homology(lc::LefschetzComplex, subc::Cells, subc0::Cells)`](@ref)
  expects an ambient Lefschetz complex specified by the argument `lc`.
  The Lefschetz complex ``X`` is then the closure of the cell list
  `subc`, while the subcomplex ``Y`` is given by the closure of the
  cell list `subc0`. These closures are automatically computed by the
  function.

Both versions of [`relative_homology`](@ref) return the relative 
homology as a vector `betti` of Betti numbers, where `betti[k]`
is the Betti number in dimension `k-1`. Notice also that the
necessary cell list arguments have to be variables of the type
`Cells = Union{Vector{Int},Vector{String}}`, i.e., they can be
given in either label or index form. Finally, in both versions
of this function, one can also specify the optional argument
`algorithm`, which selects the method used for computing relative
homology. It has the same options as [`homology`](@ref).

![Sample simplicial complex](img/lefschetzex2.png)

In order to briefly illustrate the different usages of the command
[`relative_homology`](@ref), we consider again the simplicial
complex with vertices `A` to `H` shown in the figure of the sample
simplicial complex, which can be generated using the commands

```julia
labels2 = ["A","B","C","D","E","F","G","H"]
simplices2 = [["A","B"],["A","F"],["B","F"],["B","C","G"],["D","E","H"],["C","D"],["G","H"]]
sc2 = create_simplicial_complex(labels2,simplices2)
```

If we identify the vertices ``\mathrm{A}`` and ``\mathrm{E},``
then an additional loop is created along the bottom of the original
simplicial complex. This leads to the following relative homology.

```julia
julia> relative_homology(sc2, ["A","E"])
3-element Vector{Int64}:
 0
 3
 0
```

Note that the ``0``-th Betti number becomes zero, since these
identified vertices are considered as zero in the chain
group ``C_0(X,Y).``
On the other hand, if we consider the boundary of the triangle
``\mathrm{DEH}`` as the subcomplex ``Y,`` then one obtains the
following result.

```julia
julia> relative_homology(sc2, ["DE","DH","EH"])
3-element Vector{Int64}:
 0
 2
 1
```

Again, the ``0``-th Betti number is reduced by one. But this time,
the first Betti number does not change, as no new holes are created.
Nevertheless, collapsing the boundary of the triangle to a point
does create a cavity, and therefore the ``2``-nd Betti number is
now one. One can also just consider the closure of the triangle 
``\mathrm{BCG}`` as a Lefschetz complex ``X,`` and use its
boundary as subcomplex ``Y.`` In this case, the relative
homology is as follows.

```julia
julia> relative_homology(sc2, ["BCG"], ["BC","BG","CG"])
3-element Vector{Int64}:
 0
 0
 1
```

This is the reduced homology of a two-dimensional sphere,
which is the topological space obtained from the quotient
space ``X / Y.``
As our final example, consider the closed edge ``\mathrm{AB}``
as Lefschetz complex ``X,`` and the vertex ``\mathrm{B}`` as
subcomplex ``Y,`` then the relative homology of the pair
``(X,Y)`` is given by

```julia
julia> relative_homology(sc2, ["AB"], ["B"])
3-element Vector{Int64}:
 0
 0
 0
```

In this case, all Betti numbers are zero. This can also be
seen by recalling that this relative homology is isomorphic
to the relative homology of the two-element Lefschetz complex
which consists only of the edge ``\mathrm{AB}`` and the
vertex ``\mathrm{A}{:}``

```julia
julia> homology(lefschetz_subcomplex(sc2, ["A","AB"]))
2-element Vector{Int64}:
 0
 0
```

Note that one obtains a Betti number vector of length
two, since this subcomplex has dimension one.

## Homology Generators

The Betti numbers tell us how many independent holes a Lefschetz
complex ``X`` has, but not where they are. Recall from the discussion
of the simplicial complex from the tutorial that the class of the
cycle ``c_1 = \mathrm{AB} + \mathrm{BC} + \mathrm{AC}`` is the unique
nonzero element of ``H_1(X)`` over ``GF(2).`` In this sense, the cycle
``c_1`` describes the location of the hole. This leads to the
following notion.

!!! tip "Definition: Homology generators"
    Let ``X`` be a Lefschetz complex over the field ``F,`` and let
    ``k \ge 0.`` A collection of ``k``-cycles
    ``z_1, \ldots, z_m \in Z_k(X)`` is called a *set of homology
    generators in dimension ``k``*, if the homology classes
    ``z_1 + B_k(X), \ldots, z_m + B_k(X)`` form a basis of the vector
    space ``H_k(X).`` In particular, one then has ``m = \beta_k(X).``

Homology generators are far from unique. If ``z_1`` is a generator,
then ``z_1 + b`` is another one for every ``b \in B_k(X).``
In addition, one can always replace a basis by any other basis of the
same vector space. In the example from the tutorial, both ``c_1`` and
``c_1 + c_2`` are generators of ``H_1(X),`` since they represent the
same homology class. For a complex with many cells, the cycles that
an algorithm finds can be quite different from the shortest possible
ones. Finding small, or in some sense optimal, generators is a hard
problem of its own, and it is not addressed by the functions of this
section.

In [ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl),
homology generators are computed by the functions
[`homology_generators`](@ref) and [`relative_homology_generators`](@ref).
They accept the same forms of arguments as [`homology`](@ref) and
[`relative_homology`](@ref), respectively.

- The method `homology_generators(lc)` computes generators of the
  homology of the Lefschetz complex `lc`.
- The method `homology_generators(lc, subc)` computes generators of
  the homology of the locally closed subset `subc` of `lc`, which can
  be given in index or label form. This is the homology of `subc`
  itself, considered as a Lefschetz complex, and not the homology of
  `lc` relative to `subc`. If `subc` is closed, the generators are
  cycles of the subcomplex `subc`, and they may well be boundaries in
  `lc`. As explained in the section on [Relative Homology](@ref), if
  `subc` is the difference ``X \setminus Y`` of closed sets
  ``Y \subset X,`` then these are generators of the relative homology ``H_k(X,Y).`` An error is
  raised if `subc` is not locally closed.
- The method `relative_homology_generators(lc, subc)` computes
  generators of the relative homology of the pair
  ``(\mathrm{lc}, \mathrm{cl}\,\mathrm{subc}),`` in the same way
  as the method `relative_homology(lc, subc)`.
- The method `relative_homology_generators(lc, subc, subc0)` computes
  generators of the relative homology of the pair
  ``(\mathrm{cl}\,\mathrm{subc}, \mathrm{cl}\,\mathrm{subc0}),``
  in the same way as the method `relative_homology(lc, subc, subc0)`.

In all four cases, the functions return a vector `gens` of sparse
matrices of type [`SparseMatrix`](@ref), whose length is one more than
the dimension of `lc`. The matrix `gens[k+1]` contains the generators
in dimension ``k`` as its columns, i.e., it has one column for every
generator. Its rows are indexed by all cells of the complex `lc`, and
the entries of a column are the coefficients of the generator. Since
a cycle of a large complex usually involves only a small fraction of
its cells, these matrices are very sparse. The number of
columns of `gens[k+1]` is the Betti number ``\beta_k,`` and the
cells of the ``j``-th generator can be found with the command
`lc.labels[sparse_get_nz_column(gens[k+1], j)]`. The coefficients
are contained in the vector `sparse_get_column(gens[k+1], j)`, which
has one entry for every cell of `lc`. As for the other homology
functions, the optional argument `algorithm` selects the method.
The default `algorithm = "morse"` uses Morse reductions, while
`algorithm = "matrix"` uses the standard matrix reduction algorithm.

Note that the generators are cycles in the sense of the boundary
matrix of `lc`, and this can easily be checked. If `gens` contains
generators of the homology of the whole complex, then the product
`lc.boundary * gens[k+1]` is the zero matrix. For a subset `subc`,
the same is true after removing all rows of this product which do
not belong to `subc`. Similarly, the generators computed by
[`relative_homology_generators`](@ref) are relative cycles. They are
supported in the locally closed set
``\mathrm{cl}\,\mathrm{subc} \setminus \mathrm{cl}\,\mathrm{subc0},``
or in ``\mathrm{lc} \setminus \mathrm{cl}\,\mathrm{subc}`` for the
method with two arguments, and their boundaries vanish on this set.

**Example 1: An annulus.** We begin with an annulus, which is created
from the triangulation of the square ``[0,12]^2`` by
[`create_simplicial_rectangle`](@ref). We keep all triangles whose
barycenter has a distance between ``2.5`` and ``5.5`` from the center
of the square, together with their faces. This gives a closed subset
`annulus` of the square, which consists of ``1000`` of its ``1777``
cells.

```julia
ec = create_simplicial_rectangle(12, 12, euclidean=true)
bary(k) = sum(ec.coords[k]) / length(ec.coords[k])
rad(k) = sqrt(sum((bary(k) .- [6.0, 6.0]).^2))
ann = [k for k in 1:ec.ncells if ec.dimensions[k] == 2 && 2.5 <= rad(k) <= 5.5]
annulus = lefschetz_closure(ec, ann)
```

As expected, the annulus is connected and has one hole. Its homology
generators are computed by

```julia
julia> gens = homology_generators(ec, annulus);

julia> [g.ncol for g in gens]
3-element Vector{Int64}:
 1
 1
 0

julia> ec.labels[sparse_get_nz_column(gens[1], 1)]
1-element Vector{String}:
 "0908c"

julia> length(sparse_get_nz_column(gens[2], 1))
29
```

The generator in dimension zero is a single vertex, namely the center
of the unit square ``[9,10] \times [8,9],`` and the one in dimension
one is a cycle which consists of ``29`` edges. Both are shown in the
figure of the annulus generator. The cycle goes once around the hole,
as it has to, but it is not the shortest such cycle. This illustrates
that the generators are not unique, and that the algorithm makes no
attempt to find small ones.

![The annulus (light blue) and its generators in dimension zero (green dot) and one (red)](img/gen_annulus.png)

**Example 2: The torus.** The function [`simplicial_torus`](@ref)
creates the triangulation of the two-dimensional torus from
[munkres:84a; Figure 6.4](@cite). It is shown as a net in the figure
of the torus generators, i.e., as a square whose opposite sides are
identified. The vertices on the boundary of the square appear several
times, for example, the vertex ``\mathrm{a}`` is in all four corners.
Over the field ``GF(2)`` one obtains

```julia
julia> sc = simplicial_torus(2);

julia> gens = homology_generators(sc);

julia> [g.ncol for g in gens]
3-element Vector{Int64}:
 1
 2
 1

julia> sc.labels[sparse_get_nz_column(gens[2], 1)]
4-element Vector{String}:
 "23"
 "2c"
 "3b"
 "bc"

julia> sc.labels[sparse_get_nz_column(gens[2], 2)]
4-element Vector{String}:
 "3b"
 "3e"
 "ab"
 "ae"
```

The two cycles in dimension one are shown in the figure of the torus
generators. Since the boundary edges appear twice in the net, they are
drawn twice. The first cycle runs from ``\mathrm{c}`` on the bottom
side through ``\mathrm{2}`` and ``\mathrm{3}`` to ``\mathrm{b}`` on
the top side, and then along the top edge back to ``\mathrm{c},`` which
is identified with the vertex ``\mathrm{c}`` on the bottom side. Thus,
it goes once around the torus in the vertical direction. Similarly,
the second cycle goes once around the torus in the horizontal
direction, since it leaves the square on the right side through the
edge ``\mathrm{3e},`` and comes back on the left side through the edge
``\mathrm{ae},`` from where it runs along the bottom edge
``\mathrm{ab}`` back to ``\mathrm{b}.`` Note that both cycles share the edge ``\mathrm{3b},``
and that they are nevertheless independent in homology. The generator
in dimension two is the sum of all ``20`` triangles of the torus, i.e.,
it is the *fundamental cycle* of the torus, and a generator in
dimension zero is the vertex ``\mathrm{b}.``

![The two generators in dimension one of the torus](img/gen_torus.png)

Over the rationals, the generators in this example are chains with
coefficients ``\pm 1.`` For `sc = simplicial_torus(0)` one obtains the same cells
as before, but the coefficients now encode the orientation of the
edges along the cycle.

```julia
julia> sc = simplicial_torus(0);

julia> gens = homology_generators(sc);

julia> c = sparse_get_column(gens[2], 1);

julia> [(sc.labels[k], c[k]) for k in sparse_get_nz_column(gens[2], 1)]
4-element Vector{Tuple{String, Rational{Int64}}}:
 ("23", 1)
 ("2c", 1)
 ("3b", -1)
 ("bc", 1)
```

**Example 3: Dependence on the field.** For the projective plane,
the homology depends on the field. Its triangulation from
[`simplicial_projective_plane`](@ref) is shown in the figure of the
projective plane generator, where this time opposite points on the
boundary of the square are identified, i.e., the vertex ``\mathrm{a}``
in the lower left corner is identified with the vertex ``\mathrm{a}``
in the upper right corner. Over ``GF(2)`` the Betti numbers are given
by ``1,`` ``1,`` and ``1,`` and there is a generator in every
dimension.

```julia
julia> rp = simplicial_projective_plane(2);

julia> gens = homology_generators(rp);

julia> [g.ncol for g in gens]
3-element Vector{Int64}:
 1
 1
 1

julia> rp.labels[sparse_get_nz_column(gens[2], 1)]
4-element Vector{String}:
 "23"
 "2c"
 "3b"
 "bc"
```

The cycle in dimension one starts at the vertex ``\mathrm{b}`` on the
top side of the square, and it runs vertically down through the
vertices ``\mathrm{3}`` and ``\mathrm{2}`` to the vertex
``\mathrm{c}`` on the bottom side. Since this vertex is identified
with the vertex ``\mathrm{c}`` on the top side, the cycle closes up
along the boundary edge ``\mathrm{bc},`` which appears both on the
top side and on the bottom side of the square. Denote this cycle
by ``z.``
In contrast to the torus, the cycle ``z`` goes around a hole which
disappears when it is traversed twice, and this is why the result
depends on the field.

![The generator in dimension one of the projective plane over GF(2)](img/gen_projective.png)

To see this, orient all triangles in the square counterclockwise and
add them up. In the boundary of this sum, every edge inside the square
appears twice, once in each direction, and therefore cancels. An edge
on the boundary of the square, however, is identified with the
opposite edge, and both copies are traversed in the same direction.
Thus the boundary of the sum of all triangles equals ``2 w,`` where
``w`` is the closed path which runs once along half of the boundary of
the square, from the vertex ``\mathrm{a}`` in the lower left corner to
the vertex ``\mathrm{a}`` in the upper right corner. Since ``z`` and
``w`` go around the same hole, they differ only by a boundary, with suitable orientations, and
therefore also ``2 z`` is a boundary, see
[munkres:84a; Section 6](@cite). The two fields now behave differently:

- Over ``GF(2)`` we have ``2 z = 0,`` so the above statement contains
  no information. In fact, ``z`` is not a boundary, as the computation
  shows. Moreover, the sum of
  all triangles is a cycle, since its boundary ``2 w`` vanishes, and
  it generates the homology in dimension two.
- Over the rationals one can divide by ``2.`` If ``2 z`` is the
  boundary of a chain ``c,`` then ``z`` is the boundary of
  ``c / 2.`` So ``z`` is no longer a generator, and the hole
  disappears. Moreover, the sum of all triangles has the
  nonzero boundary ``2 w.`` Changing the orientations of some
  triangles does not help, since the edges inside the square only
  cancel if neighboring triangles are oriented in the same way. Thus
  there is no cycle in dimension two, which reflects the fact that the
  projective plane is not orientable.

Correspondingly, over the rationals there is only the generator in
dimension zero.

```julia
julia> rp = simplicial_projective_plane(0);

julia> [g.ncol for g in homology_generators(rp)]
3-element Vector{Int64}:
 1
 0
 0
```

**Example 4: Generators of Conley indices.** If `subc` is a
Morse set of a multivector field, then the method
`homology_generators(lc, subc)` computes generators of its Conley
index, since the Conley index of an isolated invariant set ``S`` is
the homology of the locally closed set ``S`` itself. For the Forman
vector field from [`example_forman2d`](@ref), see the section on
[A Planar Forman Vector Field](@ref) in the chapter on
examples, the Morse set of the periodic orbit gives

```julia
julia> lc, mvf = example_forman2d();

julia> M = ["F", "G", "I", "J", "FG", "FI", "GJ", "IJ"];

julia> gens = homology_generators(lc, M);

julia> lc.labels[sparse_get_nz_column(gens[2], 1)]
4-element Vector{String}:
 "FG"
 "FI"
 "GJ"
 "IJ"
```

i.e., the generator in dimension one is the periodic orbit itself.
Similarly, the generators of the Morse sets ``\{\mathrm{ADE}\}`` and
``\{\mathrm{EF}\},`` whose Conley indices are concentrated in
dimensions two and one, are the cells ``\mathrm{ADE}`` and
``\mathrm{EF}.`` In these cases the generators are not cycles of
``X,`` but only relative cycles, since their boundaries are not zero.
Their boundaries, however, lie in the mouths of the Morse sets.

The same can be seen in a larger example. Consider the planar vector
field `cyclevf` from the chapter on
[Strong Isolation and Periodicity](@ref),
which has an attracting periodic orbit, the circle of radius one
around the point ``(2,2),`` and an unstable focus at its center. Its
finest strongly accumulating multivector field on a triangulation of
the square ``[0,4]^2`` is computed via

```julia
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
genp = homology_generators(ec, ms[1])
genf = homology_generators(ec, ms[4])
```

The first Morse set `ms[1]` consists of ``2152`` cells and has the
Conley index ``(1, 1, 0)`` of an attracting periodic orbit, while the
fourth one `ms[4]` consists of ``153`` cells and has the Conley index
``(0, 0, 1)`` of the unstable focus. The other two Morse sets have
trivial Conley index. The generator in dimension one of the periodic
orbit is a cycle of ``47`` edges, which goes once around the focus. The
generator in dimension two of the focus is the sum of all ``56``
triangles of its Morse set. Its boundary is a nonzero cycle of ``16``
edges, which lies in the mouth of the Morse set, i.e., the generator
is a relative cycle of the pair consisting of the closure and the
mouth. Both generators are shown in the figure of the Morse set
generators.

![The Morse set of the periodic orbit (light orange) with its generator in dimension one (red), and the generator in dimension two of the focus (light blue) with its boundary (blue)](img/gen_periodic.png)

**Example 5: Relative homology generators.** For the pair
``(X,Y)`` of a Lefschetz complex ``X`` and a closed subcomplex ``Y,``
the function [`relative_homology_generators`](@ref) computes
generators of the relative homology ``H_k(X,Y).`` These are chains in
``X \setminus Y`` whose boundaries lie in ``Y,`` and in contrast to
the cycles of ``X`` they can start and end in ``Y.`` To see this,
consider again the simplicial complex `sc2` with the vertices
``\mathrm{A}`` to ``\mathrm{H}`` from the section on
[Relative Homology](@ref). Identifying the two vertices
``\mathrm{A}`` and ``\mathrm{E}`` leads to the relative Betti numbers
``(0,3,0),`` and the corresponding generators are

```julia
julia> gens = relative_homology_generators(sc2, ["A","E"]);

julia> [sc2.labels[sparse_get_nz_column(gens[2], j)] for j in 1:3]
3-element Vector{Vector{String}}:
 ["AB", "AF", "BF"]
 ["AB", "BC", "CD", "DE"]
 ["AB", "BG", "EH", "GH"]
```

The first generator is the cycle of ``X`` around the hollow triangle
``\mathrm{ABF}.`` The other two
generators, however, are paths from ``\mathrm{A}`` to ``\mathrm{E},``
one along the bottom of the complex and one through the vertices
``\mathrm{G}`` and ``\mathrm{H}.`` Their boundary is
``\mathrm{A} + \mathrm{E},`` which is zero in the relative chain group
``C_0(X,Y).`` Once the endpoints are identified, both paths become
loops. The difference of the two paths is a cycle of ``X`` which
goes around the hole bounded by ``\mathrm{C},`` ``\mathrm{D},``
``\mathrm{G},`` and ``\mathrm{H}.`` Note that one obtains something completely
different with the command `homology_generators(sc2, ["A","E"])`.
It computes generators of the homology of the set
``\{\mathrm{A}, \mathrm{E}\}`` itself, considered as a Lefschetz
complex, i.e., the two vertices ``\mathrm{A}`` and ``\mathrm{E}`` as
generators in dimension zero.

Similarly, if ``Y`` is the boundary of the triangle ``\mathrm{DEH},``
then the relative Betti numbers are ``(0,2,1),`` and one obtains

```julia
julia> gens = relative_homology_generators(sc2, ["DE","DH","EH"]);

julia> [sc2.labels[sparse_get_nz_column(gens[2], j)] for j in 1:2]
2-element Vector{Vector{String}}:
 ["AB", "AF", "BF"]
 ["BC", "BG", "CD", "GH"]

julia> sc2.labels[sparse_get_nz_column(gens[3], 1)]
1-element Vector{String}:
 "DEH"
```

The generator in dimension two is the triangle ``\mathrm{DEH},``
whose boundary lies in ``Y,`` and which becomes a sphere once its
boundary is collapsed to a point. In dimension one, the Betti number
is the same as for ``X`` itself. Nevertheless, the second generator
is not the cycle around the hole bounded by ``\mathrm{C},``
``\mathrm{D},`` ``\mathrm{G},`` and ``\mathrm{H},`` but a path from
``\mathrm{D}`` to ``\mathrm{H}.`` In ``H_1(X,Y),`` these two chains
represent the same class, since they differ by the boundary of the
triangle ``\mathrm{BCG}`` and the edge ``\mathrm{DH},`` which lies
in ``Y.`` All six generators are shown in
the figure of the relative homology generators.

![Relative homology generators of the sample simplicial complex, where the closed subcomplex Y is shown in purple. In the top row, Y consists of the vertices A and E, and in the bottom row, Y is the boundary of the triangle DEH](img/gen_relative.png)

**How the generators are computed.** The algorithm `"matrix"` applies
the standard reduction algorithm of [edelsbrunner:harer:10a](@cite) to
the boundary matrix of the complex, and it keeps track of the column
operations in a basis matrix. If a column of the boundary matrix
reduces to zero, then the corresponding column of the basis matrix
is a cycle. The cycles of all such columns whose cells are not paired
with a later cell by the reduction form a set of homology generators. This is simple, but both the
time and the memory grow quickly with the size of the complex.

The default algorithm `"morse"` is based on discrete Morse theory,
as in [harker:etal:14a](@cite). A Morse matching pairs most cells of
the complex, and the remaining critical cells form a much smaller
Morse complex with the same homology. The matchings are applied
repeatedly, until no further reduction is possible, and then the
generators of the small final complex are computed with the matrix
algorithm. Finally, every generator is lifted back to the original
complex through the chain equivalences between the complexes of
consecutive reduction steps, see [harker:etal:14a; Theorem 3.10](@cite)
and [harker:etal:21a](@cite). In each step, a cycle ``z`` of the Morse
complex is mapped to the cycle ``\varphi(z) = z + \gamma(\partial z),``
where ``\gamma`` adds multiples of matched cells along gradient paths
in such a way that the boundary of the lifted chain vanishes. These
lifts are computed with the same algorithm that is used for the
reductions themselves.

The following table compares [`homology_generators`](@ref) with the
computation of the Betti numbers by [`homology`](@ref) for some larger
complexes over ``GF(2),`` in the columns labeled "Betti numbers"
and "generators", respectively. Both functions used the Morse reduction
algorithm, and the computations were performed sequentially with
Julia 1.13. The last column contains the memory allocated by
[`homology_generators`](@ref).

| complex                                        | cells     | Betti numbers | generators | memory  |
|:---------------------------------------------- | ---------:| -------------:| ----------:| -------:|
| closure of a planar periodic orbit Morse set   | 167,560   | 0.29 s     | 0.26 s | 202 MB |
| closure of a periodic orbit Morse set in 3D    | 594,066   | 1.63 s     | 1.26 s | 852 MB |
| three-dimensional torus, ``32^3`` triangulated cubes | 851,968   | 2.43 s     | 2.31 s | 1,373 MB |
| planar annulus, ``1200 \times 300`` squares    | 2,162,400 | 5.07 s     | 4.26 s | 2,728 MB |

In all of these cases, the generators are not more expensive than the
Betti numbers. The matrix algorithm, on the other hand, is already
slower for complexes with ``100{,}000`` to ``250{,}000`` cells. For the
three-dimensional torus with ``16^3`` cubes and ``106{,}496`` cells it
needs ``0.34`` s and ``304`` MB, compared to ``0.16`` s and ``165`` MB
for the Morse algorithm. For the planar annulus with ``400 \times 100``
squares and ``240{,}800`` cells, the difference is ``1.85`` s and
``994`` MB, compared to ``0.34`` s and ``303`` MB, and it grows with the
size of the complex. The matrix algorithm should therefore only be used
for small complexes, or as an independent check.

## Persistent Homology

Even though the notion of persistence is not strictly necessary
for the study of combinatorial topological dynamics, the package
[ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl)
provides rudimentary support for the computation of persistence
intervals for filtrations of Lefschetz complexes. A detailed
introduction to persistence can be found in the book
[edelsbrunner:harer:10a](@cite), and we briefly provide an
intuitive definition and some examples below.

Persistent homology is concerned with the creation and destruction
of topological features in a sequence of nested Lefschetz complexes.
More precisely, consider the sequence of Lefschetz complexes

```math
   X^{(1)} \subset X^{(2)}
   \subset \ldots \subset X^{(n)} ,
```

where we assume that ``X^{(k)}`` is closed in ``X^{(n)}`` for 
all ``1 \le k < n.`` This is called a *filtration* of Lefschetz
complexes. As we have seen above, every one of the complexes
``X^{(k)}`` has associated homology groups, and the notion of
persistence is concerned with how these groups change as ``k``
is increased from ``1`` to ``n.`` More precisely, this is
based on the following intuition.

- For ``k = 1,`` the Betti numbers of the Lefschetz complex
  ``X^{(1)}`` describe how many nontrivial holes the complex
  has in each dimension. Each of these holes is represented
  by a cycle which generates the associated homology class.
  One then says that each of these homology classes is
  *born* at ``k=1.``
- As one passes from the complex ``X^{(k)}`` to the 
  complex ``X^{(k+1)},`` for ``k = 1,\ldots,n-1,`` these
  Betti numbers can change in a number of ways.
  - A new homology class is created in ``X^{(k+1)},`` which
    leads to an increase in the corresponding Betti number.
    As before, this means that a new homology class
    is *born* at level ``k+1.``
  - A homology class that was present in ``X^{(k)}``
    is no longer present in ``X^{(k+1)}.`` On the one hand,
    this could be the result of the merging of two separate
    topological features, such as for example two
    separate connected components of the complex
    ``X^{(k)}`` which become one connected component
    in ``X^{(k+1)}.`` On the other hand, the corresponding
    hole in the complex could have been filled in through
    the introduction of cells in the set difference
    ``X^{(k+1)} \setminus X^{(k)}.`` In either case,
    we say that the homology class *died* at level ``k+1.``
- The *persistent homology* associated with this filtration
  then consists of a collection of *persistence intervals*
  for each dimension. All of these intervals are of the form
  ``[b,d),`` where ``b`` denotes the *birth time* and ``d``
  the *death time* of a topological feature. Note that some
  homology classes might still be present in the homology of
  the final Lefschetz complex ``X^{(n)},`` and in this case
  one obtains an interval of the form ``[b,\infty),`` i.e.,
  the *feature never dies*.

With the above intuitive description one usually can work
out the collection of persistence intervals for small and
simple examples. There is, however, one final ambiguity
that has to be resolved. Suppose that two topological
features are born at times ``b_1`` and ``b_2,`` and they
merge to a single feature at time ``d.`` Which of these
survives into the next complex, and which dies? In this
situation, the *elder rule* applies, which says that the
older feature persists. Thus, if ``b_1 \ge b_2,`` then 
one obtains the persistence interval ``[b_1,d),`` while
the death time ``e`` in the interval ``[b_2,e)`` will be
determined by a later level, i.e., we have ``e > d.``

In order to illustrate this informal definition, we consider
the filtration given by the four simplicial complexes shown
in the four figures of the complexes in the filtration. All of
these are subcomplexes of, and the
last one is equal to, one of our earlier examples.

![The 1-st complex in the filtration](img/persistence1.png)
![The 2-nd complex in the filtration](img/persistence2.png)
![The 3-rd complex in the filtration](img/persistence3.png)
![The 4-th complex in the filtration](img/persistence4.png)

In this simple example, the persistence intervals in each
dimension can be determined easily.

- **Dimension 0**: The first complex has one connected 
  component. A second component, namely the vertex
  ``\mathrm{H},`` is added in ``X^{(2)}.`` Both of these 
  components merge in ``X^{(3)},`` and no additional
  components are created. In view of the elder rule, this
  gives the two persistence intervals ``[1,\infty)``
  and ``[2,3).``
- **Dimension 1**: The first hole is created in ``X^{(2)},``
  given by the cycle ``\mathrm{AB} + \mathrm{AF} +
  \mathrm{BF}.`` Moreover, in ``X^{(3)}`` the hole determined
  by the chain ``\mathrm{DE} + \mathrm{DH} + \mathrm{EH}``
  is added to the mix. Finally, in ``X^{(4)}`` the latter hole
  is removed through filling in the triangle ``\mathrm{DEH},``
  while the hole bounded by the cycle ``\mathrm{CD} + \mathrm{DH} +
  \mathrm{CG} + \mathrm{GH}`` is created. This gives the
  unbounded persistence intervals ``[2,\infty)`` and
  ``[4,\infty),`` as well as the bounded one ``[3,4).``
- **Dimension 2**: None of the complexes form any cavities,
  and therefore there are no persistence intervals in 
  dimension two.

In [ConleyDynamics.jl](https://almost6heads.github.io/ConleyDynamics.jl),
there are two functions that provide basic persistence functionality.

- The function [`persistent_homology`](@ref) computes the persistence
  intervals, and it is usually invoked using the command
  `pinf, ppairs = persistent_homology(lc, filtration)`.
  It expects two arguments. The first is an underlying
  Lefschetz complex `lc` of type [`LefschetzComplex`](@ref), which has
  to be the complex ``X^{(n)}`` in the above notation. The second
  argument `filtration` is of type `Vector{Int}` and has to have
  length `lc.ncells`. For each cell index, it contains the integer
  level ``k`` of the the first complex ``X^{(k)}`` in which the
  cell appears. The function returns two vectors, `pinf` and `ppairs`,
  each of which have length `1 + lc.dim`, and which contain
  the following information.
  - `pinf[k]` contains a vector of birth times for all unbounded
    persistence intervals in dimension ``k-1.`` It is an empty
    vector if no such intervals exist.
  - `ppairs[k]` contains a vector of pairs `(b,d)` for each of the
    bounded persistence interval ``[b,d)`` in dimension ``k-1.``
    Again, this vector is empty if no such intervals exist.
  Note that the integer vector `filtration` has to contain every
  integer between ``1`` and ``n`` at least once, and only these
  integers. An error is raised if this is not the case, or if the
  resulting subcomplexes ``X^{(k)}`` are not closed.
  This function also accepts the optional argument `algorithm`,
  which selects the method used for computing persistent
  homology. It has the same options as [`homology`](@ref).
  For filtrations with a few large levels, the parallelized
  algorithm `pmorse` can be faster than `morse` if Julia is
  started with multiple threads, see the section
  [When Parallelization Pays Off](@ref) for an example.
- The function [`lefschetz_filtration`](@ref) is meant to simplify
  the construction of the argument `filtration`, especially
  in the situation that ``X^{(n)}`` is a proper subcomplex of some
  ambient Lefschetz complex ``X.`` The function is invoked using
  the form `lcsub, filtration = lefschetz_filtration(lc, partialfil)`.
  The argument `lc` contains the Lefschetz complex ``X.`` The 
  argument `partialfil` has the type `Vector{Int}` and is of length
  `lc.ncells`. For each cell index `j` it contains an integer
  `partialfil[j]` between ``0`` and ``n.`` If the cell appears first
  in complex ``X^{(k)},`` then `partialfil[j] = k`. This time, however,
  not all cells have to be specified, since the function automatically
  computes the complex closure at every level. Clearly, this means
  that the final complex is the closure of all cells with positive
  `partialfil`-values, and this can be a proper subcomplex of `lc`.
  The function therefore returns this subcomplex `lcsub`, together
  with a filtration `filtration` which satisfies the requirements
  of the function [`persistent_homology`](@ref).

We close this section with two examples illustrating these 
functions. As first example, we consider the filtration
given above, which consists of four simplicial complexes.
In this case the persistence can be computed using the 
commands.

```julia
labels     = ["A","B","C","D","E","F","G","H"]
simplices  = [["A","B"],["A","F"],["B","F"],["B","C","G"],["D","E","H"],["C","D"],["G","H"]]
sc         = create_simplicial_complex(labels,simplices)
filtration = [1,1,1,1,1,2,1,2,
              1,2,1,2,1,1,1,1,3,3,4,
              1,4]
pinf, ppairs = persistent_homology(sc, filtration)
```

The first three lines establish the simplicial complex
``X^{(4)},`` while the next command defines the filtration.
For easier reading, we used different lines for the cells of each
dimension. Finally, the last command computes the persistence
intervals. The unbounded ones have the birth times

```julia
julia> pinf
3-element Vector{Vector{Int64}}:
 [1]
 [2, 4]
 []
```

while the bounded ones are given by

```julia
julia> ppairs
3-element Vector{Vector{Tuple{Int64, Int64}}}:
 [(2, 3)]
 [(3, 4)]
 []
```

This is in accordance with our earlier observations. Notice also
that the Betti numbers of the final complex ``X^{(4)}`` in the
filtration can easily be determined via

```julia
julia> length.(pinf)
3-element Vector{Int64}:
 1
 2
 0
```

With the second example we illustrate the use of the function
[`lefschetz_filtration`](@ref). For this, suppose that the ambient
Lefschetz complex ``X`` is the final simplicial complex in the
filtration of the previous example. Within this complex, we 
consider the following new filtration.

- The complex ``X^{(1)}`` is the closure of ``\{ \mathrm{CD},
  \mathrm{GH} \}.``
- The complex ``X^{(2)}`` is the closure of ``X^{(1)} \cup
  \{ \mathrm{BC}, \mathrm{BG}, \mathrm{DEH} \}.``
- The complex ``X^{(3)}`` is the closure of ``X^{(2)} \cup
  \{ \mathrm{BCG} \}.``

The persistent intervals of this filtration can be determined
using the following commands.

```julia
labels    = ["A","B","C","D","E","F","G","H"]
simplices = [["A","B"],["A","F"],["B","F"],["B","C","G"],["D","E","H"],["C","D"],["G","H"]]
sc        = create_simplicial_complex(labels,simplices)
tmpfil    = fill(Int(0),sc.ncells)
tmpfil[sc.indices["CD"]]  = 1
tmpfil[sc.indices["GH"]]  = 1
tmpfil[sc.indices["BC"]]  = 2
tmpfil[sc.indices["BG"]]  = 2
tmpfil[sc.indices["DEH"]] = 2
tmpfil[sc.indices["BCG"]] = 3
scsub, filtration = lefschetz_filtration(sc, tmpfil)
psinf, pspairs = persistent_homology(scsub, filtration)
```

The unbounded persistence intervals have birth times

```julia
julia> psinf
3-element Vector{Vector{Int64}}:
 [1]
 [2]
 []
```

while the bounded persistence intervals are

```julia
julia> pspairs
3-element Vector{Vector{Tuple{Int64, Int64}}}:
 [(1, 2)]
 []
 []
```

Their correctness can immediately be established.

As we mentioned earlier, more information on persistence can be found
in [edelsbrunner:harer:10a](@cite), which also contains a detailed 
discussion of the implemented persistence algorithm in the context
of simplicial complexes. Further examples of persistence computations
for general Lefschetz complexes are given in [dlotko:wanner:18a](@cite).

## [References](@id refhomology)

See the [full bibliography](@ref References) for a complete list
of references cited throughout this documentation. This section cites
the following references.

```@bibliography
Pages = ["homology.md"]
Canonical = false
```

