# Conley Theory Functions

## Multivector Fields

```@docs
create_mvf_hull
mvf_information
mvf_length
mvf_critical
mvf_regular
mvf_is_acyclic
mvf_forward_orbit
mvf_backward_orbit
mvf_neighborhood
extract_multivectors
```

## Multivector Fields via Flows

```@docs
create_planar_mvf
create_spatial_mvf
planar_transitions
spatial_transitions
planar_nontransverse_edges
mvf_dual_set
mvf_dual
create_strong_mvf
create_planar_strong_mvf
create_spatial_strong_mvf
mvf_is_strongly_accumulating
strong_isoblock_sets
```

The following internal function is not exported. It implements the
original merging procedure of Justin Thorpe, and it serves as an
independent cross-check of [`create_strong_mvf`](@ref) in the tests.

```@docs
ConleyDynamics.strong_mvf_dual_merging
```

## Multivector Digraphs and Periodic Orbits

```@docs
mvf_digraph
cyclic_partition_bfs
cyclic_partition_angular
mvf_with_singletons
check_cyclic_conditions
check_brick_lyapunov
cyclic_local_cycles
cyclic_partition_circular
cyclic_nonwinding_cycles
```

## Conley Index Computations

```@docs
isoinvset_information
conley_index
morse_sets
morse_interval
restrict_dynamics
remove_exit_set
```

## Isolating Blocks

```@docs
largest_isoblock
IsoblockDetails
invariant_part
isoblock_component
```

## Connection Matrix Computation

```@docs
connection_matrix
cm_reduce_dlms24!
cm_reduce_dhl26!
cm_reduce_hms21
cm_reduce_pmorse26
```

## Forman Vector Fields

```@docs
forman_critical_cells
forman_all_cell_types
forman_conley_maps
forman_comb_flow
forman_stab_flow
forman_gpaths
forman_path_weight
chain_vector
chain_support
```

