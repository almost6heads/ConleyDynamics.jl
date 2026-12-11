export SimplicialComplexPlot, CubicalComplexPlot,
       SimplicialMorsePlot, CubicalMorsePlot,
       MVFPlot, MVRegionPlot

"""
    SimplicialComplexPlot

Wrapper type for plotting a planar simplicial complex via Plots.jl.

Constructed automatically by `plot_simplicial`, but instances can
also be passed directly to `Plots.plot`.
"""
struct SimplicialComplexPlot
    complex  :: EuclideanComplex
    mvf      :: CellSubsets
    pdim     :: Vector{Bool}
    labeldir :: Vector{Float64}
    labeldis :: Float64
end

"""
    CubicalComplexPlot

Wrapper type for plotting a planar cubical complex via Plots.jl.
"""
struct CubicalComplexPlot
    complex :: EuclideanComplex
    mvf     :: CellSubsets
    pdim    :: Vector{Bool}
end

"""
    SimplicialMorsePlot

Wrapper type for plotting a planar simplicial complex with Morse sets via
Plots.jl.
"""
struct SimplicialMorsePlot
    complex      :: EuclideanComplex
    morsesets    :: CellSubsets
    pdim         :: Vector{Bool}
    ci           :: Bool
    addcritical  :: Bool
end

"""
    CubicalMorsePlot

Wrapper type for plotting a planar cubical complex with Morse sets via Plots.jl.
"""
struct CubicalMorsePlot
    complex      :: EuclideanComplex
    morsesets    :: CellSubsets
    pdim         :: Vector{Bool}
    ci           :: Bool
    addcritical  :: Bool
end

"""
    MVFPlot

Wrapper type for plotting a multivector field on a planar complex via Plots.jl.
Each multivector is rendered as a stadium (pill) shaped region.
"""
struct MVFPlot
    complex      :: EuclideanComplex
    mvf          :: CellSubsets
    pdim         :: Vector{Bool}
    tubefac      :: Float64
    mvfcolors    :: Vector{String}
    mvfalpha     :: Float64
    addcritical  :: Bool
    ci           :: Bool
end

"""
    MVRegionPlot

Wrapper type for plotting a single multivector on a planar complex via Plots.jl.
The multivector is rendered as an inflated convex hull per maximal cell.
"""
struct MVRegionPlot
    complex  :: EuclideanComplex
    mv       :: Vector{Int}
    pdim     :: Vector{Bool}
    tubefac  :: Float64
    mvfcolor :: String
    mvfalpha :: Float64
end

# Stub functions activated when Plots.jl is loaded as a weak dependency.
# Methods are added by ConleyDynamicsPlotsExt.

"""
    plot_simplicial(ec::EuclideanComplex; kwargs...) -> Plots.Plot

Plot a planar simplicial complex. Requires `using Plots` before
`using ConleyDynamics`.

The optional keyword arguments are as follows.
- `mvf::CellSubsets=[]`: Forman vector field to overlay (arrows + critical
  cells)
- `labeldir::Vector{<:Real}=[]`: label directions per cell (0=E,1=N,2=W,3=S)
- `labeldis::Real=0.05`: label offset in data-space units
- `pdim::Vector{Bool}=[true,true,true]`: which dimensions (0,1,2) to draw
"""
function plot_simplicial end

"""
    plot_cubical(ec::EuclideanComplex; kwargs...) -> Plots.Plot

Plot a planar cubical complex. Requires `using Plots` before
`using ConleyDynamics`.

The optional keyword arguments are as follows.
- `mvf::CellSubsets=[]`: multivector field to overlay (arrows +
  critical-cell dots)
- `pdim::Vector{Bool}=[true,true,true]`: which dimensions (0,1,2) to draw
"""
function plot_cubical end

"""
    plot_simplicial_morse(ec::EuclideanComplex, morsesets::CellSubsets;
                          kwargs...) -> Plots.Plot

Plot a planar simplicial complex with Morse sets highlighted.

Requires `using Plots` before `using ConleyDynamics`.

The optional keyword arguments are as follows.
- `pdim::Vector{Bool}=[false,true,true]`: which dimensions (0,1,2) to draw
- `ci::Bool=false`: color Morse sets by their Conley index
- `addcritical::Bool=false`: when true, cells absent from morsesets are
  shown as implicit singletons
"""
function plot_simplicial_morse end

"""
    plot_cubical_morse(ec::EuclideanComplex, morsesets::CellSubsets;
                       kwargs...) -> Plots.Plot

Plot a planar cubical complex with Morse sets highlighted.

Requires `using Plots` before `using ConleyDynamics`.

The optional keyword arguments are as follows.
- `pdim::Vector{Bool}=[false,true,true]`: which dimensions (0,1,2) to draw
- `ci::Bool=false`: color Morse sets by their Conley index
- `addcritical::Bool=false`: when true, cells absent from morsesets are
  shown as implicit singletons
"""
function plot_cubical_morse end

"""
    plot_simplicial_mvf(ec::EuclideanComplex, mvf::CellSubsets;
                        kwargs...) -> Plots.Plot

Plot a planar simplicial complex with multivector field regions shaded.
Each multivector is rendered as a single colored region, inset from
cell boundaries so adjacent multivectors are visually distinct.
Requires `using Plots` before `using ConleyDynamics`.

The optional keyword arguments are as follows.
- `pdim::Vector{Bool}=[true,true,true]`: which dimensions to show in background
- `tubefac::Real=0.05`: tube half-width as fraction of average edge length
- `mvfcolor::Union{String,Vector{String}}="darkorange"`: color(s) for
  multivector regions; a single string applies to all, a vector cycles
  through multivectors in order
- `mvfalpha::Real=0.3`: fill opacity (0.0 = transparent, 1.0 = opaque)
- `addcritical::Bool=true`: when true, cells absent from the MVF are shown
  as implicit singletons
- `ci::Bool=false`: color each multivector by its Conley index instead of
  using `mvfcolor`
"""
function plot_simplicial_mvf end

"""
    plot_cubical_mvf(ec::EuclideanComplex, mvf::CellSubsets;
                     kwargs...) -> Plots.Plot

Plot a planar cubical complex with multivector field regions shaded.
Requires `using Plots` before `using ConleyDynamics`.

The optional keyword arguments are as follows.
- `pdim::Vector{Bool}=[true,true,true]`: which dimensions to show in background
- `tubefac::Real=0.05`: tube half-width as fraction of average edge length
- `mvfcolor::Union{String,Vector{String}}="darkorange"`: color(s) for
  multivector regions
- `mvfalpha::Real=0.3`: fill opacity (0.0 = transparent, 1.0 = opaque)
- `addcritical::Bool=true`: when true, cells absent from the MVF are shown
  as implicit singletons
- `ci::Bool=false`: color each multivector by its Conley index instead of
  using `mvfcolor`
"""
function plot_cubical_mvf end

"""
    plot_simplicial_mv(ec::EuclideanComplex, mv; kwargs...) -> Plots.Plot

Plot a single multivector on a planar simplicial complex background.
The multivector is rendered as an inflated convex hull of barycenters,
one hull per maximal cell of the multivector.
Requires `using Plots` before `using ConleyDynamics`.

`mv` may be a `Vector{Int}` (cell indices) or `Vector{String}` (cell labels).

The optional keyword arguments are as follows.
- `pdim::Vector{Bool}=[true,true,true]`: which background dimensions to draw
- `tubefac::Real=0.05`: inflation radius as fraction of average edge length
- `mvfcolor::String="darkorange"`: X11 color name for the region
- `mvfalpha::Real=0.3`: fill opacity (0.0 = transparent, 1.0 = opaque)
"""
function plot_simplicial_mv end

"""
    plot_cubical_mv(ec::EuclideanComplex, mv; kwargs...) -> Plots.Plot

Plot a single multivector on a planar cubical complex background.
See `plot_simplicial_mv` for details.
"""
function plot_cubical_mv end

export plot_simplicial, plot_cubical,
       plot_simplicial_morse, plot_cubical_morse,
       plot_simplicial_mvf, plot_cubical_mvf,
       plot_simplicial_mv, plot_cubical_mv

# Isolating block plots

export IsoblockPlot, ISOBLOCK_COLORS,
       plot_isoblock, plot_isoblock!

"""
    ISOBLOCK_COLORS

Colors of the isolating block plots, from the color-blind safe palette
of Okabe and Ito. They are given as hex strings for the roles `:inv`
(the invariant part), `:block` (the rest of the block), `:exit` (the
exit set), `:A` and `:B` (the multivectors which meet the sets `A`
and `B`), as well as `:other` (the multivectors outside the block).
"""
const ISOBLOCK_COLORS = (inv = "#0072B2", block = "#56B4E9", exit = "#000000",
                         A = "#009E73", B = "#D55E00", other = "#BBBBBB")

"""
    IsoblockPlot

Wrapper type for plotting an isolating block on a planar complex via
Plots.jl.

Constructed automatically by `plot_isoblock`. All cell sets are given
by indices, and `mvs` contains all multivectors, including the singletons.
"""
struct IsoblockPlot
    complex :: EuclideanComplex
    set     :: Vector{Int}
    inv     :: Vector{Int}
    A       :: Vector{Int}
    B       :: Vector{Int}
    mvs     :: Vector{Vector{Int}}
    tubefac :: Float64
end

"""
    plot_isoblock(ec::EuclideanComplex, S::Cells; kwargs...) -> Plots.Plot

Plot an isolating block `S` of a multivector field on a planar simplicial
or cubical complex. Requires `using Plots` before `using ConleyDynamics`.

Every multivector is drawn as a region, as in `plot_simplicial_mvf`, and
it is colored by its role, depending on whether it belongs to the
invariant part of `S`, to the rest of `S`, or lies outside of `S`. The exit set of `S`, i.e., its
closure minus `S`, is drawn as cells. The multivectors which meet `A`
are outlined, and the ones which meet `B` are outlined and filled. If
`S` is not a union of multivectors, then the multivectors which are only
partly in `S` are cross-hatched as "split". The colors are given by
[`ISOBLOCK_COLORS`](@ref), and the legend names the roles.

The optional keyword arguments are as follows.
- `mvf::CellSubsets=[]`: the multivector field, nontrivial multivectors only
- `A::Cells=Int[]`, `B::Cells=Int[]`: the cells which were required in,
  respectively excluded from the block
- `inv=:auto`: the invariant part, computed by [`invariant_part`](@ref)
  for `:auto`, or given as cells, or `nothing` to not distinguish it
- `tubefac::Real=0.08`: radius of the multivector regions, relative to
  the average edge length

All other keyword arguments, such as `size`, `title`, or `legend`, are
passed to `Plots.plot`.
"""
function plot_isoblock end

"""
    plot_isoblock!([p,] ec::EuclideanComplex, S::Cells; kwargs...)

Add an isolating block to an existing plot, see [`plot_isoblock`](@ref).
"""
function plot_isoblock! end
