
# Tip: Release Notes

Did you know you can add release notes too? Just add markdown formatted text
underneath the comment after the text "Release notes:" and it will be added to
the registry PR, and if TagBot is installed it will also be added to the release
that TagBot creates. i.e., you could add a "## Breaking Changes" header with a
description, etc.

*******************************************************************************

@JuliaRegistrator register

Release notes:

## v0.9.2 (December 10, 2026)

This release adds homology and cohomology generators, as well as circular
coordinates, which can be used to divide the Morse set of a periodic orbit
into sectors. For more details, see the new section `Homology Generators`
in the chapter on homology, and the new chapter `Cohomology` in the manual.

* New functions `homology_generators` and `relative_homology_generators`,
  which compute cycles whose homology classes form a basis of the homology
  of a Lefschetz complex, of a locally closed set, or of a pair. The
  generators of each dimension are returned as the columns of a sparse
  matrix. By default they are computed with Morse reductions, and the
  standard matrix algorithm is available as an alternative.
* New functions `cohomology_generators` and
  `relative_cohomology_generators`, which compute cocycles whose
  cohomology classes form a basis of the cohomology, in the same format.
* New function `circular_coordinates`, which turns a cocycle in dimension
  one into a map from a closed subcomplex to the circle. The map is
  obtained from the harmonic representative of the cocycle, which is
  computed by the method of conjugate gradients, with optional weights on
  the edges.
* New function `cyclic_partition_circular`, which divides a set of
  multivectors, such as a Morse set with the Conley index of a periodic
  orbit, into sectors of a circular coordinate. The result can be passed
  to `check_cyclic_conditions`. In contrast to the existing partitions, it
  needs neither a center nor seeds, and it works in any dimension.
* New function `cyclic_nonwinding_cycles`, which finds the cycles of a
  digraph along which a circular parameter does not wind around the
  circle. Such cycles violate hypothesis (C4) of `check_cyclic_conditions`
  for the sectors of the parameter, and their multivectors can be merged
  with `create_strong_mvf`.
* `persistent_homology` now uses the Morse reduction algorithm by default,
  which is usually faster for large complexes. The persistence intervals
  are now sorted in every dimension, so that the result does not depend
  on the algorithm, and an unknown algorithm leads to an `ArgumentError`.
* The manual was revised throughout, and its PDF version no longer has
  text in the margins.

This release contains no breaking changes.

## v0.9.1 (December 6, 2026)

This release adds the computation of large isolating blocks for
multivector fields. For more details, see the new chapter `Isolating
Blocks` in the manual.

* New function `largest_isoblock`, which finds a large isolating block,
  i.e., a locally closed and V-compatible set, which contains a given
  set of cells and avoids another one. For the trivial multivector field
  the result is optimal. For general multivector fields the function
  returns a feasible block together with an upper bound, which is
  reported by the new type `IsoblockDetails`. The block can be chosen
  to be largest with respect to the number of cells, the measure of the
  cells, or user-defined weights.
* New function `invariant_part`, which determines the invariant part of
  an arbitrary set of cells.
* New function `isoblock_component`, which extracts the connected
  components of an isolating block which meet a given set.
* New function `cell_measures`, which computes the lengths, areas, and
  volumes of the cells of a `EuclideanComplex`.
* New functions `plot_isoblock` and `plot_isoblock!` in the Plots.jl
  extension, which show an isolating block together with its invariant
  part, its exit set, and the multivector field on a planar complex.
  The colors are available as `ISOBLOCK_COLORS`.
* `check_cyclic_conditions` and several other functions which collect
  cells with `reduce(vcat, ...)` are faster now, since they again use
  the fast method of `reduce`.

This release contains no breaking changes.

## v0.9.0 (December 3, 2026)

This release adds strongly accumulating multivector fields and a
combinatorial criterion for the existence of periodic orbits. For more
details, see the new section `Strong Isolation and Periodicity` in the
manual. Many of the underlying ideas, as well as the starting point of the
code, are due to Justin Thorpe, see pull request #10.

* New functions `planar_transitions` and `spatial_transitions`, which
  compute the sampled dynamical transitions of a vector field.
* New functions `create_strong_mvf`, `create_planar_strong_mvf`, and
  `create_spatial_strong_mvf`, which compute the finest strongly
  accumulating multivector field and its dual. The closure of every
  multivector of such a field is a strong isolating block. The new
  functions `mvf_dual_set`, `mvf_dual`, `mvf_is_strongly_accumulating`,
  and `strong_isoblock_sets` provide duals and independent checks.
* New functions `mvf_with_singletons`, `mvf_digraph`,
  `cyclic_partition_angular`, `cyclic_partition_bfs`,
  `check_cyclic_conditions`, `check_brick_lyapunov`, and
  `cyclic_local_cycles` for checking the hypotheses of the criterion
  for periodic orbits.
* New example `example_ouroboros`, which shows that the closure of a
  multivector of an accumulating multivector field need not be a strong
  isolating block.
* `create_planar_mvf` and `create_spatial_mvf` accept the new keyword
  `npts` for the number of sample points, and `create_planar_mvf` also
  the keyword `nontransverse`. The planar vertex test is more precise now,
  since it no longer loses small components of the vector field.

This release contains no breaking changes.

## v0.8.2 (November 20, 2026)

Bug fix release

## v0.8.1 (November 5, 2026)

Faster `create_mvf_hull` and `remove_exit_set`

## v0.8.0 (October 24, 2026)

Finally, meshing in 3d has arrived! This release adds new functionality
which is triggered by the weak dependencies `TetGen.jl` and `Gmsh.jl`.
For more details, see the new section on `3d Meshing` in the manual.

This release contains no breaking changes.

## v0.7.25 (October 15, 2026)

More speed improvements for the central underlying algorithms.

## v0.7.24 (October 10, 2026)

Various speed improvements:

* `conley_index` now works locally on the given set and accepts 
  the keywords `algorithm` (including the new `rank`) and `validate`.
* `lefschetz_subcomplex` accepts `validate` and no longer scans the 
  whole boundary matrix.
* `morse_sets` is now close to linear in the size of the complex.
* `restrict_dynamics` is now linear in the size of the complex 
  and accepts the keyword `validate`.

## v0.7.23 (September 17, 2026)

* Added top-layer functions for Morse strata of acyclic
  partitions, specifically, `is_top_layer`, `stratum_top_layer`,
  as well as `construct_ap_stratum_top`.

## v0.7.22 (August 29, 2026)

* Speed improvements for `mvf_forward_orbit` and `mvf_backward_orbit`.
* Fixed Documenter asset warning.

## v0.7.21 (August 19, 2026)

Bug fix release

## v0.7.20 (August 6, 2026)

* Added `stratum_reachability`, which is multi-step atomic-refinement
  reachability.
* Added `plot_morse_reachability`, which provides Hasse-style plot for
  stratum reachability.
* Various manual changes.

## v0.7.19 (July 30, 2026)

* Added acyclic partition construction (`construct_ap_space`)
  over arbitrary Lefschetz complexes.
* Added single-stratum targeting (`construct_ap_stratum`) and Morse-vector
  stratification (`morse_vector`).
* Added atomic-refinement coverage analysis (`stratum_partition`,
  `stratum_adjacency`, `block_rho`, `block_split_deltas` and friends).
* Added a Hasse-diagram visualization (`plot_morse_strata`).

## v0.7.18 (July 29, 2026)

Bug fix release

## v0.7.17 (July 21, 2026)

Bug fix release

## v0.7.16 (May 17, 2026)

Small documentation tweaks.

## v0.7.15 (May 16, 2026)

Added `create_golden_ratio_rectangle` function for adaptive mesh generation
based on rectangle subdivisions.

## v0.7.14 (May 15, 2026)

Bug fix release

## v0.7.13 (May 13, 2026)

Bug fix release

## v0.7.12 (May 9, 2026)

- Added `DelaunayTriangulation.jl` helper function `delaunay_points_add_split_segs`.
- Added geometry helper function `split_segments`.
- Updated the documentation.

## v0.7.11 (May 8, 2026)

- Added `delaunay_points_add_nodes`.
- More detailed explanations of the `DelaunayTriangulation.jl` extensions usage,
  particularly regarding constrained interior curves.
- Small bug fixes.

## v0.7.10 (May 7, 2026)

- Add `DelaunayTriangulation.jl` as a weak dependency.
- Added `delaunay_to_simplicial` to convert a Delaunay mesh
  to the simplicial complex format `EuclideanComplex`.
- Added `delaunay_points_bnd_rectangle` and `delaunay_points_add_segment`
  to aid with the boundary and constraint edges specifications in
  `DelaunayTriangulation.jl`.

## v0.7.9 (April 23, 2026)

- Added `ci` coloring for trivial Conley index `[0,0,0]`.
- Added `ci` flag to `plot_simplicial_mvf` and `plot_cubical_mvf`.
- Minor tweaks to the manual.

## v0.7.8 (April 22, 2026)

- Significant extensions to the visualization part of the manual.
- Minor tweaks to the `Plots.jl`-based plotting functions.

## v0.7.7 (April 21, 2026)

- Added new plotting capabilities based on `Plots.jl`. These
  are still in a preliminary state, but fully functional.
- Changed the functionality of `mvf_neighborhood` slightly.

## v0.7.6 (April 15, 2026)

- Added the function `lefschetz_is_simplicial`.
- Added the functions `lefschetz_is_cubical` and `lefschetz_is_subcubical`,
  as well as `is_cube_label`.
- Changed the sparse matrix sparsity output to include fewer
  significant digits.
- Added new method to `lefschetz_to_euclidean`.

## v0.7.5 (April 12, 2026)

This version does not include any breaking changes, but it does
contain major changes to the code base:

- Introduced a new complex type `EuclideanComplex` which has
  coordinate information incorporated for every cell. This can
  be used for plotting and multivector field creation from flows.
- Both `EuclideanComplex` and `LefschetzComplex` are subtypes
  of the new abstract type `AbstractComplex`.
- All functions have been modified to accept a complex of
  type `AbstractComplex`.
- Plotting functions have obtained new signatures to work with
  the `EuclideanComplex` type. These new functions enable one
  to plot subcomplexes, even if some lower-dimensional cells
  have been removed from higher-dimensional cells in the process.
- The old plotting functions are still present. Therefore, no
  breaking changes have been introduced. However, the old signatures
  will be removed in a future release, after a transition period.
- All other functions the used to require a vertex coordinate
  argument have gained a new method which draws this information
  from the coordinate field of a `EuclideanComplex`.

## v0.7.4 (April 10, 2026)

- Added `mvf_forward_orbit` and `mvf_backward_orbit`
- Added `mvf_neighborhood`
- Added `cellsubsets_to_cells`

## v0.7.3 (April 9, 2026)

Another maintenance release: Speed improvements

## v0.7.2 (April 8, 2026)

Maintenance release: Bound checking speedup and added error message to plot functions

## v0.7.1 (April 7, 2026)

Maintenance release: Added index bounds checking to SparseMatrix access functions

## v0.7.0 (April 6, 2026)

This release does not contain any breaking changes. But the 
following functionality has been added since release 0.6.0:

- Added the multivector functions `mvf_length`, `mvf_critical`,
  `mvf_regular`, and `mvf_is_acyclic`.
- Added the function `lefschetz_neighbors` which determines
  all cells that can be added to a cell subset without
  increasing its number of connected components.
- Added the functions `sparse_basis_kernel` and `sparse_basis_range`
  to find bases for kernel and range of a sparse matrix.
- Added `sparse_solve` to find a particular solution of a sparse
  linear system.
- Added the functions `sparse_rref` and `sparse_rref!` to
  compute the reduced row Echelon form of a sparse matrix,
  as well as `sparse_is_rref` to test for it.
- Added additional methods to `sparse_from_full` and `sparse_size`.

With the help of my dear friend Claude, I also made the following
changes:

- Added boundary matrix validation to the `LefschetzComplex`
  creation. While this is now the default, it can be suppressed
  in guaranteed-valid paths via a keyword parameter.
- Expanded the test suite with per-module test files.
- Extended and reorganized the manual.

## v0.6.3 (April 2, 2026)

- Added the function `mvf_is_acyclic`.
- Added the function `lefschetz_neighbors` which determines
  all cells that can be added to a cell subset without
  increasing its number of connected components.

## v0.6.2 (March 31, 2026)

- Added the functions `sparse_basis_kernel` and `sparse_basis_range`
  to find bases for kernel and range of a sparse matrix.
- Added `sparse_solve` to find a particular solution of a sparse
  linear system.
- Added the test `sparse_is_rref`.

## v0.6.1 (March 30, 2026)

- Added the functions `sparse_rref` and `sparse_rref!` to
  compute the reduced row Echelon form of a sparse matrix.
- Added a method to `sparse_from_full`, which allows for
  an integer vector argument and creates a sparse matrix
  in column form.
- Added the function `sparse_size` with only one imatrix
  argument, which returns the number of rows and columns
  of the matrix as a pair.

## v0.6.0 (March 24, 2026)

This release does not contain any breaking changes. But the 
following functionality has been added since release 0.5.0:

- There are now four different algorithms implemented for the
  computation of connection matrices.
- There are now three different algorithms implemented for the
  computation of persistence.
- New functions for the treatment of Forman gradient vector
  fields such as `forman_conley_maps`, `forman_critical_cells`,
  and `forman_all_cell_types`.
- New functions for sparse matrices include concatenation
  functions, `sparse_diagonal`, and `sparse_transpose`.
  In addition, the output format based on `sparse_show` has
  been improved.
- A number of functions have been rewritten for speed, and 
  parallelized whenever possible.

## v0.5.8 (March 22, 2026)

- Added the function `sparse_diagonal`.
- Reorganized the sparse matrix section of the manual and for the API.

## v0.5.7 (March 21, 2026)

- Added the function `sparse_hvcat`.
- Added the function `sparse_hvncat`.
- Added the function `sparse_cat`.
- One can now use Julia's block matrix notation
  to form large sparse matrices using smaller blocks.

## v0.5.6 (March 19, 2026)

- Added the function `sparse_vcat`.
- Added new methods to `Base.hcat` and `Base.vcat` so that the 
  concatenation functions can use the usual short array syntax.

## v0.5.5 (March 19, 2026)

- Added the function `sparse_transpose`.
- Added the function `sparse_hcat`.

## v0.5.4 (March 11, 2026)

- Changed the output format for sparse matrices.
- Added the function `forman_conley_maps`.
- Added the helper functions `forman_critical_cells` and `forman_all_cell_types`.

## v0.5.3 (March 5, 2026)

- Some under-the-hood speed improvements.
- There are now three different algorithms implemented
  for the computation of homology and persistent homology.
- There are an additional two algorithms for the
  computation of connection matrices.

## v0.5.2 (March 4, 2026)

Changed the algorithm default.

## v0.5.1 (March 3, 2026)

Some quick additions.. :-)

## v0.5.0 (February 28, 2026)

This release does not contain any breaking changes. But the 
following functionality has been added since release 0.4.0:

- The connection matrix can now be computed with two different
  algorithms. In addition to the original `DLMS24` algorithm,
  one can now also use the faster `DHL26` algorithm. The latter
  one is now the default.
- Added the function `forman_gpaths` to find all gradient paths in
  a Forman gradient vector field.
- Added `forman_path_weight`, which computes the weight of a Forman
  gradient path.
- Added `lefschetz_filtration_mvf` to determine the multivector field
  associated with a filtration on a Lefschetz complex.
- Added `cellsubset_distance` to determine the distance from a cellsubset
  to a given point, provided coordinates for the vertices are provided.
- Added `cellsubset_planar_area` to compute the area of a cellsubset
  in a planar Lefschetz complex. This function does allow for 2-cells
  that are polygonal.

## v0.4.4 (February 26, 2026)

Bug fix release..

## v0.4.3 (February 26, 2026)

- Added the function `forman_gpaths` to find all gradient paths in
  a Forman gradient vector field.
- Added `forman_path_weight`, which computes the weight of a Forman
  gradient path.
- Added the helper functions `scalar_multiply` and `scalar_add` to allow
  for easier computations in the underlying field.

## v0.4.2 (February 19, 2026)

- Added `lefschetz_filtration_mvf` to determine the multivector field
  associated with a filtration on a Lefschetz complex.
- Added `cellsubset_distance` to determine the distance from a cellsubset
  to a given point, provided coordinates for the vertices are provided.
- Added `cellsubset_planar_area` to compute the area of a cellsubset
  in a planar Lefschetz complex. This function does allow for 2-cells
  that are polygonal.

## v0.4.1 (February 16, 2026)

Maintenance release: Unified float argument type declarations

## v0.4.0 (February 15, 2026)

This release does not contain any breaking changes. But the 
following functionality has been added since release 0.3.0:

- New functions for selecting cell subsets from a list
  of cell subsets, based on their location with respect to
  a rectangle or circle in the plane.
- Functions which allow for graded basis changes in Lefschetz 
  complexes.
- Functions which implement reduction pairs for Lefschetz
  complexes. These also provide the resulting chain maps
  and chain homotopies.
- Functions for computing Forman's combinatorial flow and
  its stabilization.
- Functions for generating and extracting chains for the
  underlying Lefschetz chain complexes.
- New sparse matrix functionality, such as comparison,
  computing the inverse, and printing with row and 
  column labels.

## v0.3.11 (February 13, 2026)

- Added `Base.show` methods for `LefschetzComplex` and `ConleyMorseCM`

## v0.3.10 (February 12, 2026)

- Added more methods to `sparse_show`. The first one allows two 
  additional arguments which provide labels for the rows and
  columns.
- In addition, if `cm` is a connection matrix, then the
  command `sparse_show(cm)` displays the connection matrix
  with the Conley index labels.

## v0.3.9 (September 18, 2025)

- Added extensions to `plot_planar_simplicial_morse` by Frank Pryor.

## v0.3.8 (September 13, 2025)

- Added `chain_vector` to create a sparse matrix representation of a
  chain by specifying only the cells in the support, and their 
  coefficents.
- Added `chain_support` to extract the cells in the support of a chain,
  which is given as a sparse vector.

## v0.3.7 (September 12, 2025)

- Added `forman_comb_flow` to compute Forman's combinatorial flow,
  and the associated chain homotopy.
- Added `forman_stab_flow` to compute Forman's stabilized combinatorial
  flow. Also in this case, the associated chain homotopy is returned.

## v0.3.6 (September 9, 2025)

- Added `sparse_is_identity` to check whether a sparse matrix is the 
  identity matrix.
- Added `sparse_is_equal` to test for equality of sparse matrices.
  This is also implemented as an extra method for the `==` operator.

## v0.3.5 (July 7, 2025)

This is the official archived version accompanying the JOSS submission.

## v0.3.4 (June 10, 2025)

- Added `compose_reductions`.
- Modified `lefschetz_newbasis_maps`.

## v0.3.3 (June 9, 2025)

- Added `lefschetz_cell_count` which provides cell counts in 
  each dimension.
- Added `lefschetz_newbasis` which constructs a new Lefschetz
  complex via a graded basis change.
- Added `lefschetz_newbasis_maps` which extends the previous
  function by also providing the involved isomorphisms.

## v0.3.2 (June 8, 2025)

- Added `sparse_inverse` to compute the inverse of a sparse matrix

## v0.3.1 (June 7, 2025)

- Added `lefschetz_reduction_maps`. It computes the reduction of a Lefschetz
  complex based on a sequence of elementary reduction pairs, but also provides
  the involved chain equivalences and chain homotopies.
- Added the new sparse matrix function `sparse_zero`, and changed the name
  of `sparse_nonzero_count` to `sparse_nz_count`.
- Modified `sparse_set_entry` in the finite field case.
- Added the helper function `scalar_inverse`.

## v0.3.0 (June 6, 2025)

This release does not contain any breaking changes. But the 
following new Lefschetz complex functionality and examples
have been added since release 0.2.0:

- Added `lefschetz_interior` to determine the interior of a Lefschetz
  complex subset, if the Lefschetz complex is interpreted as a finite
  topological space.
- Added `lefschetz_topboundary` to determine the topological boundary
  in the above setting.
- Added `example_dunce_chaos`. It constructs a Forman vector field
  on a minimal representation of the dunce hat which has a chaotic
  isolated invariant set with trivial Conley index.
- Added `example_torsion_chaos`. It constructs a Forman vector field
  on a simplicial complex with torsion which has a chaotic isolated
  invariant set with trivial Conley index, for certain values of the
  field characteristic. In addition, an associated gradient vector
  field has large entries in the connection matrix.

In addition, and in anticipation of future extensions, more sparse
matrix functions have been added:

- The functions `sparse_add`, `sparse_subtract`, and `sparse_scale`
  perform sparse matrix addition, subtraction, and scalar multiplication.
  All of these functions can also be involved using the operators
  `+`, `-`, and `*`, respectively.
- A new function `sparse_nonzero_count` determines the number of
  nonzero entries of a sparse matrix.

## v0.2.4 (June 2, 2025)

- Added documentation for the functions `example_dunce_chaos`
  and `example_torsion_chaos`.

## v0.2.3 (May 12, 2025)

- Added `example_torsion_chaos`. It constructs a Forman vector field
  on a simplicial complex with torsion which has a chaotic isolated
  invariant set with trivial Conley index, for certain values of the
  field characteristic. In addition, an associated gradient vector
  field has large entries in the connection matrix.
- The documentation for this function still has to be written.

## v0.2.2 (May 11, 2025)

- Added `example_dunce_chaos`. It constructs a Forman vector field
  on a minimal representation of the dunce hat which has a chaotic
  isolated invariant set with trivial Conley index.
- The documentation for this function still has to be written.

## v0.2.1 (March 27, 2025)

- Added `lefschetz_interior` to determine the interior of a Lefschetz
  complex subset, if the Lefschetz complex is interpreted as a finite
  topological space.
- Added `lefschetz_topboundary` to determine the topological boundary
  in the above setting.

## v0.2.0 (March 7, 2025)

This release does not contain any breaking changes. But the 
following new functionality has been added since release 0.1.0:

- A function to easily create small Lefschetz complexes over `GF(2)`.
- Reduction of Lefschetz complexes via elementary reductions.
- Basic functionality to work with filters and shallow pairs.
- New functions to create triangulations for a number of
  sample topological spaces. These are mostly for demonstration
  purposes during teaching.

## v0.1.7 (March 4, 2025)

- Added `lefschetz_information` for basic information about a
  Lefschetz complex.
- Updated the documentation.

## v0.1.6 (March 1, 2025)

- Added triangulations for the torus, the Klein bottle and the
  projective plane.
- Updated the documentation.

## v0.1.5 (February 25, 2025)

- Added `create_random_filter` to create a random injective filter.
- Added `filter_shallow_pairs` to find all shallow pairs of a filter.
- Added `filter_induced_mvf` to compute the multivector field induced
  by a filter.

## v0.1.4 (February 21, 2025)

- Added `lefschetz_reduction` to construct a smaller Lefschetz complex
  via elementary reductions.
- Added `sparse_get_nz_row` to extract all column indices corresponding
  to nonzero entries in a row.
- Added `sparse_is_zero` to check whether a sparse matrix is zero.
- Added consistency check to `create_lefschetz_gf2`.

## v0.1.3 (February 17, 2025)

- Added `create_lefschetz_gf2` function for quick Lefschetz complex creation
  over a field of characteristic 2.
- Simplified some examples in the documentation based on the new function.

## v0.1.2 (February 12, 2025)

- Fixed a rare exception in the multivector field creation

## v0.1.1 (December 7, 2024)

- Removed unnecessary test from Lefschetz complex creation for speedup reasons.
- Minor changes to the documentation.

## v0.1.0 (November 29, 2024)

This is the initial official version hosted on the general Julia registry.

