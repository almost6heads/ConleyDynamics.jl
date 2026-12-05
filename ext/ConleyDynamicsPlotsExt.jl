module ConleyDynamicsPlotsExt

using ConleyDynamics
using Colors
using Plots

include("plots_recipe_simplicial.jl")
include("plots_recipe_cubical.jl")
include("plots_recipe_simplicial_morse.jl")
include("plots_recipe_cubical_morse.jl")
include("plots_recipe_mvf.jl")
include("plots_recipe_isoblock.jl")

end
